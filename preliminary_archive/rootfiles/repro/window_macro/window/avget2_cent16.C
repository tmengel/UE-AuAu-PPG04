#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent16()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-170179.6,225.6143,964357.5);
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
   
   Double_t g_avg_et2_cent16_fx1137[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent16_fy1137[8] = { 281.3719, 2459.865, 32377.25, 157142.6, 426046.8, 825118.8, 1278732, 751225.9 };
   Double_t g_avg_et2_cent16_fex1137[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent16_fey1137[8] = { 0.418969, 4.366682, 63.09051, 320.986, 892.1233, 1759.247, 2755.127, 1635.823 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent16_fx1137,g_avg_et2_cent16_fy1137,g_avg_et2_cent16_fex1137,g_avg_et2_cent16_fey1137);
   gre->SetName("g_avg_et2_cent16");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent161137 = new TH1F("Graph_g_avg_et2_cent161137","Graph",100,0,185.8);
   Graph_g_avg_et2_cent161137->SetMinimum(1);
   Graph_g_avg_et2_cent161137->SetMaximum(907630.6);
   Graph_g_avg_et2_cent161137->SetDirectory(nullptr);
   Graph_g_avg_et2_cent161137->SetStats(0);
   Graph_g_avg_et2_cent161137->SetLineWidth(2);
   Graph_g_avg_et2_cent161137->SetMarkerStyle(20);
   Graph_g_avg_et2_cent161137->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent161137->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent161137->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent161137->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent161137->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent161137->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent161137->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent161137->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent161137->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent161137->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent161137->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent161137->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent161137->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent161137->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent161137->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent161137->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent161137->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent161137->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent161137->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent161137->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent161137);
   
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
      tex = new TLatex(0.19,0.75,"32-34%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
