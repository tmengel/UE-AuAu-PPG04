#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent34()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-3899.722,225.6143,22105.09);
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
   
   Double_t g_avg_et2_cent34_fx1155[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent34_fy1155[8] = { 39.43984, 189.7382, 1450.716, 4828.371, 10852.96, 18913.5, 27441.3, 15585.7 };
   Double_t g_avg_et2_cent34_fex1155[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent34_fey1155[8] = { 0.06795935, 0.4138325, 4.160678, 17.53576, 45.22625, 85.88912, 131.3714, 77.15769 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent34_fx1155,g_avg_et2_cent34_fy1155,g_avg_et2_cent34_fex1155,g_avg_et2_cent34_fey1155);
   gre->SetName("g_avg_et2_cent34");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent341155 = new TH1F("Graph_g_avg_et2_cent341155","Graph",100,0,185.8);
   Graph_g_avg_et2_cent341155->SetMinimum(1);
   Graph_g_avg_et2_cent341155->SetMaximum(20804.85);
   Graph_g_avg_et2_cent341155->SetDirectory(nullptr);
   Graph_g_avg_et2_cent341155->SetStats(0);
   Graph_g_avg_et2_cent341155->SetLineWidth(2);
   Graph_g_avg_et2_cent341155->SetMarkerStyle(20);
   Graph_g_avg_et2_cent341155->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent341155->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent341155->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent341155->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent341155->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent341155->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent341155->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent341155->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent341155->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent341155->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent341155->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent341155->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent341155->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent341155->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent341155->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent341155->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent341155->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent341155->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent341155->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent341155->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent341155);
   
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
      tex = new TLatex(0.19,0.75,"68-70%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
