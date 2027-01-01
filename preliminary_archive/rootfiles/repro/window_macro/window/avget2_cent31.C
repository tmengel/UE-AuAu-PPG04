#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent31()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-8038.835,225.6143,45560.06);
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
   
   Double_t g_avg_et2_cent31_fx1152[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent31_fy1152[8] = { 52.04705, 274.9406, 2380.488, 8906.89, 21444.57, 38981.93, 58165.91, 33530.02 };
   Double_t g_avg_et2_cent31_fex1152[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent31_fey1152[8] = { 0.09342671, 0.6275957, 6.929343, 30.97914, 81.93011, 157.7807, 243.5992, 143.6833 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent31_fx1152,g_avg_et2_cent31_fy1152,g_avg_et2_cent31_fex1152,g_avg_et2_cent31_fey1152);
   gre->SetName("g_avg_et2_cent31");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent311152 = new TH1F("Graph_g_avg_et2_cent311152","Graph",100,0,185.8);
   Graph_g_avg_et2_cent311152->SetMinimum(1);
   Graph_g_avg_et2_cent311152->SetMaximum(42880.12);
   Graph_g_avg_et2_cent311152->SetDirectory(nullptr);
   Graph_g_avg_et2_cent311152->SetStats(0);
   Graph_g_avg_et2_cent311152->SetLineWidth(2);
   Graph_g_avg_et2_cent311152->SetMarkerStyle(20);
   Graph_g_avg_et2_cent311152->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent311152->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent311152->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent311152->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent311152->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent311152->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent311152->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent311152->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent311152->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent311152->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent311152->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent311152->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent311152->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent311152->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent311152->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent311152->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent311152->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent311152->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent311152->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent311152->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent311152);
   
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
      tex = new TLatex(0.19,0.75,"62-64%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
