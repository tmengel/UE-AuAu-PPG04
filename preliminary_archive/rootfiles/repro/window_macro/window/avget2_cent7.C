#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent7()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-704423,225.6143,3991737);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et2_cent7_fx1128[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent7_fy1128[8] = { 807.544, 8637.954, 125267.9, 634121.9, 1748115, 3415390, 5317740, 3130230 };
   Double_t g_avg_et2_cent7_fex1128[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent7_fey1128[8] = { 0.9687113, 11.76488, 180.1895, 937.636, 2628.028, 5205.102, 8180.011, 4865.292 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent7_fx1128,g_avg_et2_cent7_fy1128,g_avg_et2_cent7_fex1128,g_avg_et2_cent7_fey1128);
   gre->SetName("g_avg_et2_cent7");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent71128 = new TH1F("Graph_g_avg_et2_cent71128","Graph",100,0,185.8);
   Graph_g_avg_et2_cent71128->SetMinimum(1);
   Graph_g_avg_et2_cent71128->SetMaximum(3756929);
   Graph_g_avg_et2_cent71128->SetDirectory(nullptr);
   Graph_g_avg_et2_cent71128->SetStats(0);
   Graph_g_avg_et2_cent71128->SetLineWidth(2);
   Graph_g_avg_et2_cent71128->SetMarkerStyle(20);
   Graph_g_avg_et2_cent71128->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent71128->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent71128->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent71128->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent71128->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent71128->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent71128->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent71128->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent71128->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent71128->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent71128->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent71128->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent71128->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent71128->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent71128->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent71128->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent71128->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent71128->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent71128->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent71128->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent71128);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"14-16%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
