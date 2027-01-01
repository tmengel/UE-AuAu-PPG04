#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent22()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-57129.36,225.6143,323739.7);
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
   
   Double_t g_avg_et2_cent22_fx1143[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent22_fy1143[8] = { 139.7701, 1016.682, 11915.68, 54607.2, 144678.5, 276996.6, 426497.8, 249768.3 };
   Double_t g_avg_et2_cent22_fex1143[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent22_fey1143[8] = { 0.2342959, 2.103057, 28.32638, 139.8248, 384.2143, 752.9043, 1174.926, 696.3487 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent22_fx1143,g_avg_et2_cent22_fy1143,g_avg_et2_cent22_fex1143,g_avg_et2_cent22_fey1143);
   gre->SetName("g_avg_et2_cent22");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent221143 = new TH1F("Graph_g_avg_et2_cent221143","Graph",100,0,185.8);
   Graph_g_avg_et2_cent221143->SetMinimum(1);
   Graph_g_avg_et2_cent221143->SetMaximum(304696.3);
   Graph_g_avg_et2_cent221143->SetDirectory(nullptr);
   Graph_g_avg_et2_cent221143->SetStats(0);
   Graph_g_avg_et2_cent221143->SetLineWidth(2);
   Graph_g_avg_et2_cent221143->SetMarkerStyle(20);
   Graph_g_avg_et2_cent221143->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent221143->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent221143->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent221143->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent221143->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent221143->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent221143->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent221143->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent221143->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent221143->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent221143->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent221143->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent221143->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent221143->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent221143->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent221143->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent221143->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent221143->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent221143->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent221143->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent221143);
   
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
      tex = new TLatex(0.19,0.75,"44-46%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
